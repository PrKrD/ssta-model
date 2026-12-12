# V04-L — Long historical reference and initial-condition memory

## Completed assessment — 12 December 2026

**The authorized historical pair and offline assessment are complete.** Production
finished naturally in its original detached invocation; no accepted interval was
rerun after the Codex interruption. All 1,916 hemisphere-month cases and all 24
predeclared numerical comparisons passed. Initialization matters strongly at the
beginning of 2008 but does **not** explain the principal variance, persistence or
spatial-structure deficiencies over the common five years. No physical reference
is promoted and no subsequent investigation is executed. Publication is completed
by the exact Git/upstream outcome in the ignored local completion receipt; this
report does not embed its own circular commit identifier.

## Definition, chronology and unchanged physics

[Configuration](../configs/v04l_long_historical_reference.toml) and the frozen
production archive define one L0 full trajectory and one fresh L_control, each
exactly zero on 1 February 1979, through 1 January 2019: **479 actual calendar
intervals and 480 retained endpoints per trajectory**. Forcing labels are February
1979–December 2018. January 1979 is only the initial-index placeholder, not an
integrated month. Both trajectories reference the same retained exact-zero files;
the common initial bytes need not be duplicated to retain both endpoint histories.

Retain annual24 turbulent reconstruction and anomalous Ekman heating, original
fixed maps and standardized full-record PCs, gamma = 16.072239642825945 W m⁻² K⁻¹,
kappa = 1000 m² s⁻¹, rho = 1025 kg m⁻³, cp = 3990 J kg⁻¹ K⁻¹, fixed late-winter H,
original masks/physical A,H,V, CNES/E3 mean transport, mass-balanced paired exchange
and zero incoming subsurface anomaly. L_control has identical forcing, damping
and diffusion but no advection or paired exchange. Its own continuous historical
reservoir supplies the full trajectory at the original physical interpolation
times; no B0 or V02-R state is spliced. Neither B0 nor B_control was rerun.

The conservative sign is unchanged:

`V dT/dt = -sum(F_out T_face) + B_up T_base - B_down T_cell`,

with `D=sum(F_out)`, `B_up=max(D,0)`, `B_down=max(-D,0)`. Upward inflow is positive.
Half-day CN/ABA, MUSCL-MC/SSPRK2, CFL ≤ 0.25 and CG relative tolerance 1e-14 remain
unchanged. No clipping, projection, forcing recentering, parameter rescue or
artificial heat constraint was applied.

### Exact source identity and limits of the historical reconstruction

Both hemispheres retain 574 consecutive original PC samples January 1979–October
2026, 24 modes, finite standardized PCs and exact original coefficient-map/basis
fingerprints. All 60 B0-overlap turbulent and anomalous Ekman fields in both
hemispheres reproduce the historical execution **exactly**, with original indexing
and units. No selected-period restandardization, refitting, EOF search or
climatology change. The first February 1979 endpoints match retained accepted
V03-B2 annual24 reference states exactly (RMS/max 0 K) for both hemispheres and
both trajectories, as read-only cross-checks, not initialization splices.

Maps/basis contain information beyond 2018. This is a conditional historical
reconstruction, not an independent real-time forecast. Long historical forcing
means and genuine historical anomalies remain intact. Temperature is fixed-layer
anomaly, **not SST**. Monthly model values are actual month-end states, **not
monthly averages**; comparisons retain the established forcing-month labels versus
Argo monthly estimates, without inventing intermediate states or erasing this
observation-time qualification.

## Restart, physical and numerical acceptance

The accepted implementation was frozen before production after 625 software tests
(including eight focused restart/calendar tests). A single exclusive writer,
fsynced no-clobber atomic case receipts and exact source/configuration/endpoint/
dependency fingerprints enforce the global contiguous control/full history.
Incomplete outputs are not accepted; incomplete evidence is archived. Fully
completed auditable candidates may be finalized without rerunning; genuine
physical/numerical failures are not automatically retried. Production, analysis,
verification and publication are separately resumable. The one producer PID 2363
finished; no second writer or integration resume was launched during closeout.
All 1,916 receipt links were freshly checked under an exclusive verification lock.

All 24 bounded half-versus-quarter-day checks passed at 1979-02, 1980-02, 1990-02,
2000-02, 2008-02 and 2018-02, both hemispheres and trajectories. Production states
were not replaced by reference checks. Worst comparison errors were RMS
0.000846959 K, p99 0.004767132 K and maximum 0.005959201 K, below the original
0.005/0.01/0.05 K limits. Across every accepted case, maximum physical residual
2.9521e-9 W m⁻² and relative 1.0029e-14 pass the original 1e-6 W m⁻²/1e-10 guards;
CFL maximum 0.2411666233, cellwise tendency closure 2.4148e-15 K, independent source
energy relative error 9.299e-16, damping/paired-energy error 3.566e-16 and independent
control-boundary import error 2.700e-16. Shared-polar, finite/active and inactive-NaN,
float64 endpoint/date, signed source/damping/exchange and heat audits are retained
for every case. See `final_numerical_physical_summary.json` and the original receipts.
Numerical correctness is not physical adequacy.

## Actual February 2008 initialization and common-date memory

Primary completed forcing labels are 2008-02–2013-01, endpoint indices 349–408 in
the long record. The developed initial state on **1 February 2008 is index 348**;
the original B0/B_control initial fields on that date are verified exactly zero.
All 61 differences, including initialization separately, are retained on the
observation grid, with native maps at initialization and 12/24/36/60 intervals.
No off-by-one substitution of the first completed response for initialization.

| Completed intervals | δT area RMS K | δT volume RMS K | δC area RMS K | δC volume RMS K |
|---|---|---|---|---|
| 0 | 0.24812688 | 0.21506651 | 0.30266048 | 0.28809398 |
| 12 | 0.04000726 | 0.03821243 | 0.09726801 | 0.11667087 |
| 24 | 0.00912298 | 0.00947459 | 0.04482692 | 0.06096482 |
| 36 | 0.00289159 | 0.00335040 | 0.02418015 | 0.03526403 |
| 60 | 0.00074157 | 0.00096392 | 0.00851837 | 0.01319465 |

Here δT=L0−B0 and δC=L_control−B_control. Initial developed L0 native anomalies
range −1.11249 to +1.45486 K. The full-model native deep-H area RMS difference is
0.15325 K initially, 0.03312 K at one year, 0.01013 K at two years, 0.00422 K at
three years and 0.00133 K at five years. Deep control memory is larger at the end
(0.01699 K). The history effect remains consequential during early months but
becomes small in the full model by years two to five; no post-hoc time-to-negligible
threshold is fitted. This is not a universal pointwise exponential decay law.

Full-model native signed heat difference changes from −8.70538e20 to −5.09876e18 J;
control changes from −1.17832e21 to +2.25855e19 J. The control heat difference even
changes sign: signed heat cancellation is not disappearance of spatial memory.
Interior full-model area RMS falls from 0.24848 to 0.000439 K; end-of-window
boundary-reservoir influence and spatially varying deep relaxation remain visible.
Exact native-H, basin, front, interior, boundary-adjacent and unsupported-fringe
statistics/distributions are retained for all 61 dates. Computational native-H
classes and original observation-effective-H classes are explicitly distinct.

The actual signed artificial incoming-boundary heat over the common five years is
−3.06111e21 J in L0 versus −1.02821e21 J in B0 (difference −2.03290e21 J); a negative
imported *anomaly heat* does not mean negative water inflow. L0−B0 heat-change
increment is +8.65439e20 J. Initial heat plus accumulated **actual integrated**
ledger differences reconstructs the full 61-date δT/δC heat history to scaled errors
1.002e-14/3.777e-14, against original 1e-8 tolerance. Boundary and internal responses
compensate; L0−B0 is a combined internal-plus-boundary-history experiment, not a
unique causal attribution to either. No boundary-incompatible transport ablation.

Known local surface and surface-plus-obduction analytical decay curves applied
to the *actual* initial difference shape are retained separately in the difference
product. They omit advection, diffusion and boundary coupling: neither fitted
coupled decay constants nor bounds on full-model equilibration. One zero-start
1979 history does not prove complete independence from its 1979 initial condition.

## Same-date adequacy: original O02 geometry, not a new target

The unchanged O01-T/O02 physical-volume operator, original 22,052-cell primary
support, area weights, effective-H groups, basin/front masks and distance/directional
pairs are reused. Population temporal variance is local-mean removed; local
persistence and regional-mean persistence are separate statistics. Regional-mean
variance is not the area mean of local variances. Fixed-layer Argo uncertainty,
spatial mapping and month-end/monthly-mean mismatch are not removed by longer runs.

| Series | Global variance K² | Deep variance K² | Local lag1 | Regional lag1 | Regional variance K² | Variance-pattern r |
|---|---|---|---|---|---|---|
| Argo_A | 0.181189 | 0.159940 | 0.575925 | 0.826938 | 0.00102579 | 1.000000 |
| B0 | 0.042920 | 0.021705 | 0.793537 | 0.925296 | 0.00059819 | 0.242935 |
| L0 | 0.044352 | 0.022883 | 0.796457 | 0.923508 | 0.00058939 | 0.232551 |
| B_control | 0.060342 | 0.040635 | 0.845864 | 0.928650 | 0.00067370 | 0.392039 |
| L_control | 0.062930 | 0.046550 | 0.848712 | 0.924895 | 0.00065047 | 0.396226 |

L0 global variance increases 3.34% relative to B0 but closes only 1.04% of the
original signed global variance gap. Deep variance rises from 0.0217055 to
0.0228830 K² versus Argo 0.159940: gain 0.00117752 K², original gap 0.138234,
remaining gap **0.137057 K²**, only **0.852% gap closure**. Shallow/intermediate
L0 variances are 0.092996/0.050186 versus Argo 0.179761/0.188979 K². Neither
more variance nor longer persistence alone is improvement. Local lag1 remains
excessive; geographical variance-pattern correlation slightly worsens. Controls
have more variance and longer memory but remain deficient and are not alternatives
to the coupled physical model.

The exact finite-response identity is essential. Globally,
`Var(L0)=0.0429201301+0.00235279408−0.000920857894=0.0443520663 K²`.
The last term is **2Cov(B0,δT)**, not zero; independent variance addition would
misstate the history effect. Regional/H identities and signed mean/RMS increments
are retained. Endpoint quadratic process budgets retain covariance and the actual
process split; they do not assign independent causal shares of stationary variance.

### Spatial structure, EOFs, distribution and robustness

North Atlantic variance changes B0 0.070531→L0 0.073167 versus Argo 0.249427 K²;
North Pacific 0.084015→0.088669 versus 0.244066; South Atlantic 0.026878→0.026330
versus 0.206617; Southern Indian 0.026514→0.027704 versus 0.201085. Signed history
effects differ geographically; the Pacific developed initial lobe is prominent,
not a uniform variance scaling. All front statistics and empty/undefined cases
remain explicit in the compact records.

Spatial-distance/directional correlations are *not* geographical variance-pattern
correlations. For example, original North Atlantic boundary pairs at 200–400 km
have Argo/B0/L0 temporal correlations 0.84487/0.92734/0.92520 (86 identical pairs).
At 800–1600 km they are 0.59214/0.71186/0.70048 (31 pairs). Small changes do not
repair overcoherence; this illustration is not a global significance test.

Global leading EOF energy is Argo/B0/L0 0.0188873/0.0121670/0.0140327 K², while
explained fractions are 0.10424/0.28348/0.31639. Higher explained fraction in an
underenergetic low-rank response is not observational adequacy. Leading matched
pattern |r| changes 0.47781→0.48903; five-mode mean-squared principal-angle cosine
0.22860→0.23727 remains weak. Absolute first-five energies/fractions, signed matching,
principal angles and regional EOFs are retained. The **original pooled 2008–2018
observed basis** is also reused separately: first score variance B0→L0 changes
0.00296138→0.00248066 versus Argo 0.00270544 K², while fourth changes
0.00498758→0.00552429 versus 0.0149922. These are not new fitted forcing modes or
independent holdout validation; close first-score energy is not whole-field skill.

Global raw means Argo/B0/L0 are −0.0353249/+0.0031660/+0.0024490 K, kept separate
from centred variance and descriptive drift. Distributions retain warm/cold tails,
quantiles, extrema and histogram out-of-range mass; no clipping or omitted tails.
L0 primary native extrema −2.61633/+2.62258 K; native centred cardinal-neighbour
RMS 0.0220359 K, neighbour temporal correlation 0.995331, normalized texture
0.0749831. The original pole-excluded cardinal/2×2-stencil texture convention is
reused; frontal curvature is not automatically numerical ringing.

First-year-excluded global B0/L0/Argo variances are 0.0453413/0.0455707/0.181744 K²;
calendar-removed 0.0402148/0.0413342/0.163598; fully supported interior
0.0418872/0.0434933/0.189648. Combining first-year exclusion and calendar removal
also preserves the deficit. Excluding a year reduces but does not independently
prove absence of initialization memory. All original sensitivities retain their
own sample/pair counts, without changing primary support or selecting a favourable
metric.

### Historical experiment context (retained compact statistics only)

| Retained experiment | Same primary global variance K² |
|---|---|
| B1 | 0.053469 |
| F0 | 0.060720 |
| D0 | 0.066085 |
| D1 | 0.073237 |
| J1 | 0.258461 |
| J2-L | 0.060058 |
| J2-H | 0.033841 |

The history increment +0.001432 K² is smaller than the previously tested forcing,
diffusion or low-damping variance increments, none of which resolved multi-metric
adequacy. J1 links radiation and damping and is not uniform-gamma sensitivity;
J2 changes uniform damping only. No branch is reopened, no retired F0/J1/J2 bulk
array restored, and no old control rerun for these contextual comparisons. Their
published negative conclusions and retired-output status remain intact.

## Multiple coeval observational windows

| Window | Argo global | L0 global | Control global | Argo deep | L0 deep | Control deep |
|---|---|---|---|---|---|---|
| O02_Feb2008_60 | 0.181189 | 0.044352 | 0.062930 | 0.159940 | 0.022883 | 0.046550 |
| O02_Feb2009_60 | 0.185451 | 0.045476 | 0.061122 | 0.164877 | 0.022278 | 0.038102 |
| O02_Feb2010_60 | 0.200172 | 0.050753 | 0.069817 | 0.175931 | 0.026554 | 0.046411 |
| O02_Feb2011_60 | 0.215769 | 0.052397 | 0.077429 | 0.183507 | 0.024557 | 0.053894 |
| O02_Feb2012_60 | 0.227468 | 0.054786 | 0.080559 | 0.199517 | 0.023947 | 0.052548 |
| O02_Feb2013_60 | 0.221601 | 0.051519 | 0.070685 | 0.204295 | 0.024114 | 0.045662 |
| Argo_full2004_2018 | 0.205962 | 0.051237 | 0.080985 | 0.187280 | 0.027310 | 0.067213 |
| Argo_modern2008_2018 | 0.225972 | 0.054935 | 0.083328 | 0.200549 | 0.026522 | 0.064294 |

All variances are K², exactly matched months within each row. Original principal
Argo A/B windows are February 2008–January 2013 and February 2013–January 2018.
The six 60-month windows overlap and are not independent replications. Observed
global range 0.181189–0.227468 K² is descriptive window variability, **not a
confidence interval**; its span 0.046279 greatly exceeds the primary history
increment. L0 deep deficits remain substantial in every window, including all
180 months 2004–2018 and 132 months 2008–2018. Full-overlap local lag1 is
0.84708 L0 and 0.90451 control; exact Argo, regional, H, EOF and coherence metrics
are retained per window. Differences between these rows mix forcing realizations,
historical period, finite-window length and potential trend; only the common
L0−B0 contrast controls the 2008 initialization change. No pre-2004 observations
are fabricated.

## Resolved long-record and spectral behaviour

Primary one-sided **boxcar periodograms** remove each cell's temporal mean,
using 12 samples per nominal year on the monthly index (actual integration still
uses calendar duration). Positive-frequency real-FFT weights double interior
bins, not Nyquist; Parseval reproduces population variance. Local spectra are
area means of cell power, distinct from spectra of area-weighted regional means.
No Welch smoothing, synthetic extension or fitted spectrum. Linear detrending is
retained separately, never substituted for primary results. Absolute densities,
frequency grids, region/depth powers, band maps and complex signed cross-spectra
are retained.

Full 479-month frequency step is 12/479=0.02505219 cycles/year; longest resolved
period 39.9167 nominal years. Bands are 0<f<1/7, 1/7≤f≤1 and 1<f≤6 cycles/year,
with **5/34/200 positive bins**. A 60-month record has **no >7-year bin**: null/NaN,
not zero variability. Prefix/trailing 120/240/360 samples have 1/2/4 >7-year bins;
180-month Argo overlap has two, 132-month modern overlap one. Roughly 40 years
yields few independent long-period realizations: no validated interdecadal claim.

| Record | Series | Global variance K² | Local lag1 | >7yr K² primary | >7yr K² detrended |
|---|---|---|---|---|---|
| full479 | L0 | 0.052893 | 0.86145 | 0.012483 | 0.010917 |
| full479 | L_control | 0.086300 | 0.91733 | 0.032506 | 0.027808 |
| prefix10yr | L0 | 0.046668 | 0.83196 | 0.006546 | 0.004342 |
| prefix10yr | L_control | 0.072002 | 0.88287 | 0.016899 | 0.010523 |
| prefix20yr | L0 | 0.049977 | 0.85389 | 0.007913 | 0.007078 |
| prefix20yr | L_control | 0.078530 | 0.90486 | 0.021479 | 0.017486 |
| prefix30yr | L0 | 0.049528 | 0.85448 | 0.011911 | 0.010521 |
| prefix30yr | L_control | 0.079512 | 0.90900 | 0.029200 | 0.025373 |
| trailing10yr | L0 | 0.055963 | 0.84440 | 0.013077 | 0.005313 |
| trailing10yr | L_control | 0.084678 | 0.89853 | 0.029193 | 0.009423 |
| trailing20yr | L0 | 0.051703 | 0.85307 | 0.011614 | 0.009383 |
| trailing20yr | L_control | 0.083414 | 0.91221 | 0.028966 | 0.021627 |
| trailing30yr | L0 | 0.052663 | 0.86064 | 0.014449 | 0.013384 |
| trailing30yr | L_control | 0.085139 | 0.91647 | 0.035138 | 0.031412 |

Primary full L0/control 1–7-year variances are 0.0310823/0.0441043 K² and subannual
0.00932759/0.00968976. Full >7-year fractions are approximately 23.6%/37.7%, but
these are fractions of different total energies, not proof control is more
realistic. Most full/control variance difference occurs at lower frequencies.
Descriptive global regional-mean trends are −0.0005634/−0.0008496 K/year; local
trends can cancel regionally. Detrending removes about 12.5%/14.5% of full >7-year
local energy, and much more from trailing ten years (L0 0.013077→0.005313 K²).
Record-length/period effects are substantial. Prefix/trailing windows are subsets
of the same trajectory, not new initialization tests or independent stationary
ensembles. Native full L0 extrema −3.13415/+4.92513 K, with months/hemispheres and
heat/mean histories retained; no numerical instability was rescued or hidden.

### Compatible Argo spectral comparison

These are **identical 180-month 2004–2018** samples, with 2/13/75 positive bins
in >7yr/1–7yr/subannual bands. No forty-year model versus fifteen-year Argo power
comparison is interpreted as observational skill.

| Effective-H group | Series | >7yr K² | 1–7yr K² | Subannual K² |
|---|---|---|---|---|
| Global | Argo | 0.040709 | 0.069670 | 0.095583 |
| Global | L0 | 0.013244 | 0.029020 | 0.008973 |
| Global | L_control | 0.032434 | 0.039165 | 0.009386 |
| H_lt50 | Argo | 0.067521 | 0.076525 | 0.091524 |
| H_lt50 | L0 | 0.013079 | 0.049769 | 0.029361 |
| H_lt50 | L_control | 0.020768 | 0.072079 | 0.033009 |
| H_50_150 | Argo | 0.040343 | 0.074335 | 0.096877 |
| H_50_150 | L0 | 0.015320 | 0.033254 | 0.009703 |
| H_50_150 | L_control | 0.030277 | 0.043692 | 0.010203 |
| H_ge150 | Argo | 0.038717 | 0.056082 | 0.092481 |
| H_ge150 | L0 | 0.007555 | 0.015066 | 0.004689 |
| H_ge150 | L_control | 0.039667 | 0.023046 | 0.004500 |

Global L0/Argo absolute variance ratios are approximately 0.325 (>7yr), 0.417
(1–7yr) and 0.0939 (subannual); deep ratios 0.195/0.269/0.0507. Thus monthly
underenergy is not solely a subannual result, but evidence from two long-period
bins is limited and cannot establish general low-frequency deficiency. Modern
132-month and all six 60-month matched spectra plus detrending sensitivities are
retained. Argo full-record calendar-month anomaly construction produces near-null
annual harmonics on its complete 15-year grid; Figure 3 shows these unmodified
roundoff-level notches, not missing months or a physical ocean spectral gap.
Model month-end versus observed monthly estimates remain different temporal
operators; smoother model fields and observation mapping/errors qualify amplitude
and scale comparisons. Excess persistence is not proof of correct low-frequency
variance or teleconnection structure.

### Actual source–response relationships

Applied atmosphere and Ekman monthly K/day tendencies come from retained actual
integrated increments with actual interval durations, not a newly centred source.
For each full/primary/Argo-overlap contrast, compute
`FFT(T_end) * conjugate(FFT(source))`; integrated real part equals signed population
covariance, imaginary quadrature is retained. Full-record global local signed
covariances for L0 are +0.000370120 atmosphere, +0.000161337 Ekman, sum
+0.000531457 K²/day; control +0.000393943/+0.000181490, sum +0.000575433.
L0 >7yr combined covariance +0.0000690887 K²/day, versus control +0.000110680.
Regional-mean Ekman >7yr covariance is **negative** (L0 −1.10592e-7 K²/day), unlike
the positive local-area average: signed cancellations are retained. These are
month-end response versus applied constant-month source relationships in the
coupled system, not instantaneous feedback identification, a fitted transfer
function or independent causal process-variance attribution.

## Analysis implementation and retained failure accounting

Prepared analysis/figure drafts were reused only after production completed.
Compact aggregation stores observation-grid endpoints and actual applied sources,
not a duplicated complete native trajectory or forcing cube. Derived phase
receipts bind inputs and output fingerprints; completed valid windows were reused.

The original covariance-Gram EOF rank cutoff failed its unchanged reconstruction
guard for tiny resolved modes in the 180-month control regional fields (relative
errors about 1.5–1.9e-6). This was an **offline factorization issue**, not production
physics/numerics. Original failure log and all completed products remain unchanged.
The analysis-only recovery uses direct weighted-matrix SVD if the original guard
fails, with standard matrix-singular-value rank tolerance, the same population
covariance definition and original reconstruction <1e-10, trace and orthogonality
guards. Diagnostic SVD retained rank 179 and reconstructed to about 1.3–1.6e-15;
leading modes did not require a physics change, extra EOF search or tolerance
relaxation. Ill-conditioned analytic tests and spectral/normalization/date tests
pass. Original Gram helper/production source remains byte-identical.

Exact old/new implementation archives, hashes and window-product source versions
are retained in `analysis_source_version_accounting.json` and
`observation_product_source_versions.json`. Original completed JSON envelopes
predate the later actual-source metadata field; the sidecar supplies their exact
source version, rather than rewriting them. Definition signatures remain anchored
to the original archived scientific definition, while actual executing versions
are separately archived. All previously completed products were hash-verified
unchanged before recovery; only incomplete work continued.

## Scientific decision and exactly one next action

1. Developed 2008 initial fields are materially nonzero (~0.25 K native full-model
   area RMS), not a negligible initial perturbation.
2. Actual full-model differences attenuate strongly over the common window, while
   deep/control memory lasts longer. This does not isolate a unique boundary path
   or establish complete coupled equilibration.
3. Five-year variance, excessive persistence, overcoherence and weak geographical/
   EOF structure are not repaired. Historical initialization alone is not the
   main explanation of those tested deficiencies.
4. Deep-H underenergy remains across all coeval windows. This strengthens the
   earlier conditional adequacy result, **not definitive proof of stationary-model
   inadequacy**, a closure diagnosis, or absence of observation/forcing errors.
5. Period/length/trend conventions materially affect long-period power; long
   current-physics history is useful retained evidence, not automatically a new
   observationally validated reference.
6. Resolved low-frequency power exists, but few long-period bins, limited Argo,
   fixed-layer/temporal observation mismatch and conditional full-record forcing
   preclude validated decadal/interdecadal skill or stochastic readiness.

**One next action, recommended only:** a bounded **offline current-framework
fixed-H representation uncertainty feasibility audit**, using already retained
original containing-cell versus bilinear late-winter depth information and Argo
profile support. Quantify where the original physically motivated H uncertainty
would jointly change thermal inertia, surface/damping rates, native-H transport,
Ekman conversion, paired exchange, diffusion and the fixed-layer observation
integral/support; specify whether a coherent controlled sensitivity is feasible.
Do not fit H to amplitude, introduce seasonal H, implement a replacement, rebuild
an observational target or run a trajectory in that audit. Its deliverable would
be one quantitative depth/target consistency assessment and a go/no-go rationale,
not another mechanism search. Legacy diffusion-only interpolation sensitivity
exists, but current coupled transport/Argo-target sensitivity has not been tested
([V04-K audit](v04k_model_adequacy.md)). This unresolved fundamental architecture
assumption has higher immediate information value than reopening closed forcing,
diffusion, mean-current, anomalous-transport or uniform-damping branches. It is not
a claim that H is wrong or an arbitrary tuning knob. **Not authorized/executed here.**
Annual24, original gamma/H/CNES-E3, V02-R and the single fixed-layer architecture
remain unchanged. No V05.

## Resources, figures, preservation and reproduction

Original blocked storage planning (22.430 GB free versus **23.570 GB required**,
including 25% contingency and separate **10 GB** system headroom) is immutable in
archived predecessor report/configuration bytes. M02 separately authorized cleanup
resolved that gate; resumed preproduction measured approximately 41.5 GB free,
above preferred 30 GB. Original frozen pre-retirement representative sizes were
reused, not remeasured from retired folders. No further cleanup or L retirement.
Production command wall was **11,984.812 s** (3.329 h), core loop 11,969.818 s,
summed actual integration timers 10,620.063 s plus bounded checks 188.149 s.
Sampled RSS maximum **901,169,152 bytes** is not a lifetime peak; conservative
preflight 4–8 h/3 GB estimates remain distinct from measurements. Final retained
logical/allocated bytes and current filesystem free capacity are in the final
resource observation and completion receipt, measured after figures/analysis.

Three figure families, PNG and PDF, visually inspected without data clipping:

1. [Initial history and difference evolution](../runs/scientific_analysis/v04l_long_historical_reference/figures/family1_initial_history_difference.png).
2. [Adequacy and depth/structure](../runs/scientific_analysis/v04l_long_historical_reference/figures/family2_adequacy_depth_structure.png).
3. [Long variability and spectra](../runs/scientific_analysis/v04l_long_historical_reference/figures/family3_long_variability_spectra.png).

Full software acceptance: **629 tests passed**, lint passed and **388 Python files
formatted**. This includes original restart tests and four focused analysis tests;
completed preproduction tests and all production acceptance were not used as
substitutes for final software verification.

Retirement-aware final verification matches **all 45,360 retained non-incidental
records**, with no new scientific-input mismatch or required absence. **Six exact
present Apple .DS_Store metadata files still differ from the original M02 broad
inventory**; their original/current fingerprints and current byte copies are
explicitly retained in `incidental_metadata_accounting.json` and final verification.
The writer was not observed. These are not scientific inputs, are not treated as
retired, and do not justify a basename/prefix exemption. **The original broad M02
inventory is not reported as passing.** Its strict command and manifests remain
unchanged. Original authorized M02 registry/class/executed-ledger identities
explain only their exact retired paths; no rejected arrays restored or regenerated.
Globetest remains read-only with its original HEAD and dirty .gitignore unchanged.

Exact maintained-document accounting preserves blocked-L/K predecessors, M02's
working/published document forks, resumed preimplementation and in-progress
versions, and final successor bytes. `authorized_document_versions_completed.json`
recognizes only exact path/hash/archive/Git versions, not scientific exceptions.
The old frozen configuration intentionally retains its production-definition
status; immutable completion receipts, not configuration editing, record outcomes.

[Retained evidence directory](../runs/scientific_analysis/v04l_long_historical_reference/)
contains original full-precision states/increments, every receipt/audit, refinement
products, source versions, failed evidence, compact analyses and final preservation
proofs. Existing status is safe/read-only:

```sh
.venv/bin/python experiments/run_v04l_long_reference.py status
```

Offline analysis CLI actions `aggregate`, `primary`, `observations`, `long`,
`spectra` reuse valid completed input-bound records; `figures` deliberately refuses
to overwrite retained renderings. **Do not rerun production for closeout.**
Explicit-path publication excludes all datasets, generated runs, local receipts,
caches, credentials and unrelated changes. Exact commit/branch/remote/upstream and
cleanliness outcome belong to `completion_receipt.json`, written only after remote
verification. Historical receipts/manifests are not rewritten to claim completion.


Final measured resource observation (2026-12-12 15:47:29 UTC): retained V04-L
logical **10,063,642,937 bytes (10.064 GB)**, allocated **10,168,614,912 bytes
(10.169 GB)** over 31,655 distinct regular-file inodes; actual filesystem free
**30,121,177,088 bytes (30.121 GB)**. This observation includes analysis/figures
and archives then present; tiny later closeout receipts add metadata. Allocated
bytes are not unique reclaimable APFS extents. No output was retired or deleted.
