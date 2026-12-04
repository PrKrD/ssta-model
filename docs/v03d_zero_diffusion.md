# V03-D — Zero horizontal diffusion limiting case

**Removing explicit diffusion increases variance modestly and reduces spatial
coherence, while EOF concentration and local persistence increase slightly.**
The deep-H variance deficit remains large. Strong coastal/support-boundary
contrasts become visible without the original smoothing. The single model and
fresh control complete with original numerical/physical acceptance checks;
κ=0 remains a limiting-case diagnostic and is not recommended as the physical
reference for subsequent work.

One controlled annual24 experiment changes horizontal diffusivity from 1000 to
**0 m²/s**, relative to [V03-B2](v03b2_expanded_annual_forcing.md). A fresh
matched no-advection/no-obduction control also uses κ=0. This is an operator
removal diagnostic, not a fitted diffusivity, observational validation or default
promotion. [V02-R](v02r_fixed_layer_baseline.md) remains the original accepted
reference and annual24 remains an opt-in candidate.

## Central comparison and amplitude response

All values use the same original O02 common support, 60 completed endpoints
and population normalization. EOF5 is the first five EOFs' combined fraction.
The projected column is variance in the original first-five observed basis
directions. Local and regional lag1 are different statistics.

| Trajectory | Local variance K² | EOF5 | Mean local lag1 | Regional lag1 | Observed-basis projected K² |
|---|---:|---:|---:|---:|---:|
| V03-B2 full, κ=1000 | 0.044641 | 73.74% | 0.8093 | 0.8343 | 0.006141 |
| V03-D full, κ=0 | 0.048167 | 73.93% | 0.8115 | 0.8376 | 0.006324 |
| V03-B2 control, κ=1000 | 0.066271 | 80.68% | 0.8529 | 0.9054 | 0.007529 |
| V03-D control, κ=0 | 0.074285 | 81.85% | 0.8581 | 0.9076 | 0.007785 |
| Argo A | 0.181189 | 35.94% | 0.5759 | 0.8269 | 0.031875 |
| Argo B | 0.221601 | 38.16% | 0.5959 | 0.9037 | 0.060113 |

Removing diffusion raises full-model local temporal variance by **7.90%**
(+0.003527 K²) and control variance by **12.09%** (+0.008014 K²).
Area-mean local standard deviation changes 0.18701→0.19247 K full and
0.22076→0.22800 K control. The square root of area-mean variance has a different
normalization and rises 3.88%/5.87%. The full model still supplies only
**26.58%/21.74%** of Argo A/B variance; the new control supplies 41.00%/33.52%.

| Region/H bin | B2 full K² | D full K² | B2 control K² | D control K² |
|---|---:|---:|---:|---:|
| North Atlantic | 0.064262 | 0.074118 | 0.138823 | 0.168922 |
| North Pacific | 0.084648 | 0.090784 | 0.103838 | 0.110678 |
| South Atlantic | 0.021865 | 0.023368 | 0.030601 | 0.033598 |
| Southern Indian Ocean | 0.035862 | 0.037476 | 0.057797 | 0.064579 |
| H <50 m | 0.126211 | 0.141348 | 0.190577 | 0.226749 |
| H 50–150 m | 0.048522 | 0.052200 | 0.069813 | 0.078020 |
| H ≥150 m | 0.024855 | 0.026670 | 0.042642 | 0.046980 |

Full-model gains are 15.34% North Atlantic, 7.25% North Pacific,6.88% South
Atlantic and 4.50% Southern Indian Ocean. Shallow/deep gains are 11.99%/7.30%
full and 18.98%/10.17% control. Deep-H full variance 0.026670 K² remains far
below Argo 0.159940/0.204295 K². Shallow control variance 0.226749 K² lies
between Argo A/B 0.179761/0.239196, but that does not validate its much greater
persistence or isolated coastal extremes.

Variance-pattern correlation with the matching κ=1000 trajectory is 0.9649
full and 0.9672 control; corresponding RMS pattern changes are 0.02331/0.06499
K². D full correlation with Argo A/B is 0.3387/0.3230, compared with B2's
0.3392/0.3358: pattern agreement does not improve. Full variance is lower
than Argo on 93.71%/96.58% of common area. Original variance/distribution
estimators distinguish these local temporal quantities from pooled raw
space-time variance.

## Spatial complexity, persistence and sensitivities

The first five absolute covariance eigenvalues, K², are
`[0.011685,0.009965,0.004721,0.003871,0.002678]` for B2 full and
`[0.013044,0.010519,0.005053,0.004160,0.002831]` for D full. Their absolute
energies increase, but their combined **fraction also increases slightly**.
The control first eigenvalue rises 0.022410→0.026097 K² and EOF5 rises by 1.16
percentage points. Less local smoothing does not imply a less concentrated
global EOF spectrum. Observed-basis projected variance rises only 2.99% full
and 3.41% control and remains far below Argo.

|400–800 km coherence | B2 full → D full | B2 control → D control | Argo A / B |
|---|---:|---:|---:|
| North Atlantic | 0.755 → 0.721 | 0.771 → 0.739 | 0.461 / 0.484 |
| North Pacific | 0.785 → 0.759 | 0.803 → 0.779 | 0.475 / 0.512 |
| South Atlantic | 0.795 → 0.752 | 0.817 → 0.777 | 0.414 / 0.360 |
| Southern Indian Ocean | 0.804 → 0.767 | 0.829 → 0.805 | 0.333 / 0.334 |

At 0–100 km, North Atlantic full coherence falls 0.992→0.984, and Southern
Indian 0.993→0.984 using the unchanged O02 pairs. Across all retained adjacent
common footprints, correlation falls 0.9883→0.9784 full and 0.9905→0.9785
control, still far above Argo 0.8675/0.8639. Raw adjacent-footprint temperature
difference RMS rises 0.03931→0.05513 K full and 0.04521→0.08545 K control;
Argo gives 0.26319/0.29321 K. Native cardinal-pair RMS rises
0.02462→0.05376 K full and 0.02696→0.07329 K control. These spatial scales and
sampling designs are reported separately.

Mean local persistence changes 0.8093→0.8115 full and 0.8529→0.8581 control;
it does not move toward Argo 0.5759/0.5959. Regional lag1 changes are similarly
small. Own-window seasonal removal retains full variance 0.041060→0.044363 K²
and control 0.062328→0.070130 K²; excluding first 12 months gives
0.045635→0.049426 full and 0.065959→0.073970 control. Their combination,
regional results, seasonal EOF/projection statistics and coherence are retained.
The modest amplitude gain survives these limited sensitivities without resolving
the main discrepancies; first-year exclusion is not proof of stationarity.

Common-footprint raw p01/p99 broaden from −0.7176/+0.5584 K to −0.7428/+0.5861 K
full, and from −0.8765/+0.7787 to −0.9235/+0.8555 control. Native stage extrema
are−3.982…+7.402 K full and−3.982…+9.094 K control. Aggregated endpoint extrema
are−2.431…+5.247 K full and−3.139…+7.848 K control. Full distributions,
histograms, tails and regional diagnostics remain in the response summaries;
larger extremes do not establish physically more realistic variability.

## Grid-scale behaviour and the support-boundary limitation

Mean monthly native 2×2 alternating-contrast RMS rises 0.00262→0.01156 K full
and 0.00225→0.01314 K control. Maximum native four-neighbour contrast reaches
**4.681 K** full versus B2's 0.564 K; maximum gradient RMS is 0.340 K/100km
full and 0.491 K/100km control. The centred native neighbour-difference RMS
normalized by √(twice area-mean local variance) approximately doubles,
0.0780→0.1561 full. Sharpening is much greater than the bulk variance increase.

The largest endpoint four-neighbour contrast is **4.67485 K** at 35.625°N,
75.375°W, at the end of March 1983. The centre is active temperature support
but **outside E3 transport support**. D full/control both give 5.98244 K there;
their centre tendencies are exactly the same: turbulent +0.017854, Ekman
+0.056886, damping −0.061748 K/day, with zero applied advection, exchange and
diffusion. The adjacent eastern supported cell is 1.17107 K full versus
8.34527 K control and has a positive applied obduction rate. B2 full centre
is 1.62974 K. See the preserved
[3×3 contrast case](../runs/scientific_analysis/v03d_zero_diffusion/response/contrast_case.json)
and shared-scale maps in figure3. No boundary, mask, forcing source or anomaly
was corrected.

This directly identifies a forced unsupported-cell response and sharp contrast
across the retained transport-support boundary. It is not evidence that the
advection solver generated the centre anomaly. It is a **material model/grid
representation limitation**, distinct from a failed temporal acceptance gate.
It prevents interpreting every new short-scale feature as richer physical ocean
variability. Other spatial artifacts and unresolved frontal behaviour are not
excluded by the available checks.

The amplitude gain also persists away from partial-support footprints:
fully E3-supported common variance increases 0.043668→0.046608 K² (+6.73%).
Partially supported common footprints increase0.057161→0.068242 (+19.38%).
Native unsupported-fringe variance increases 0.059489→0.078296 full (+31.62%);
at κ=0 it equals the control there. Native nonadjacent E3-core variance also
increases 0.041535→0.044915, so the aggregate gain is not solely the isolated
fringe effect. These diagnostic subsets leave primary support unchanged;
one-cell nonadjacency does not exclude distant boundary influence.

At the developed checkpoint, half/quarter-day neighbour RMS agrees to 1.24e−7 K
and 2×2 contrast RMS to 1.23e−7 K. The largest local refinement difference across
all four gates is 0.002815 K. Native reaction-rate bounds give half-day
`dt*(gamma/(rho*cp*H)+lambda)` maxima 0.50084 north and 0.22314 south; both are
below CN's scalar sign-reversal threshold 2. Pole averaging cannot exceed the
native rate maximum. The large new approximate high-mode projections
(0.101 K model/0.896 K control) refer to the changed, now diagonal implicit
operator's localized diagnostic vector, not the old diffusion checkerboard mode.
These checks support temporal numerical acceptance; they do not establish
spatial convergence, physical validity of hot cells or absence of every artifact.

## Changed endpoint allocations and signed heat budgets

Zero-reference cumulative common-area allocations, K² over 60 intervals:

| Process | B2 full | D full | B2 control | D control |
|---|---:|---:|---:|---:|
| Turbulent forcing | +0.406028 | +0.411674 | +0.452446 | +0.465755 |
| Anomalous Ekman heating | +0.223659 | +0.229917 | +0.264145 | +0.278713 |
| Surface damping | −0.375633 | −0.412304 | −0.606601 | −0.704013 |
| Mean advection | +0.018419 | +0.025494 | 0 | 0 |
| Paired vertical exchange | −0.206204 | −0.235769 | 0 | 0 |
| Diffusion/representation projection | −0.049168 | approximately0 | −0.076094 | approximately0 |

Physical diffusion is exactly zero. Remaining representation allocations are
−2.51e−18/+2.67e−19 K² full/control; their historical channel name includes
shared-polar projection and floating-point reduce/expand roundoff. The D full
fixed-mean allocations are +0.338442,+0.180810,−0.324340,+0.021364,−0.200711 K²
for the first five processes. Source and sink allocations change together along
the altered trajectory. These allocations are not predictions or attributions
of the+0.003527 K² temporal variance gain.

Prescribed signed atmospheric/Ekman energies are unchanged from B2, respectively
+17.29202/−4.62994×10²¹ J in each trajectory. D full damping is−5.42215,
advective flux+0.40508, divergence correction+1.40220, exchange−9.79736 and
final heat change−0.75015×10²¹ J. The control damping is−11.85519 and final
heat change+0.80689×10²¹ J. Physical diffusive energy is exactly 0 J.

Full boundary import/export are +0.27818/−0.12690×10²¹ J; signed anomaly export
may be negative. Down-A departure is 8.39538×10²¹ J and split quadrature
mismatch+2.18705e17 J. Net import−export−down-A+mismatch agrees with
advective flux+divergence correction+vertical exchange. B2's advective flux
was−1.45453×10²¹ J: changed fresh-control temperatures and changed internal
states alter boundary exchanges, so this comparison is not an isolated
interior-diffusion response with fixed external reservoirs.

For D's actual A stages, normalized by original full physical volume,
quadratic external flux is+0.119155, divergence−0.024556, inflow mixing defect
−0.021287, internal spatial flux defect−0.050113 and RK quadrature defect
+5.98e−8 K², closing to net+0.023199 K². The original B2 stage norms give
net+0.018837 K² but cannot isolate its unsaved RHS defects. Nonzero numerical
spatial dissipation remains with κ=0. Its trajectory-dependent magnitude is
neither an equivalent physical κ nor an independently additive correction.

## Acceptance, costs and next scientific step

All 240 production hemisphere/month cases and four bounded reference windows
pass the original guards. Largest physical residual is 4.61e−11 W/m²
(limit1e−6), relative physical residual 2.76e−16 (1e−10), stage-relative
heat residual 8.94e−15 (1e−10), advection-relative residual 3.82e−15 (1e−10),
monthly relative heat residual 7.45e−15 (1e−8), cellwise tolerance ratio
2.12e−5 (1), and CFL 0.241167 (0.25). Independent saved-state identity agrees
within2.22e−15 K; quadratic identity within1.60e−14 K². Selected actual runtime
sources agree with direct annual24 reconstruction within1.25e−16 K/day.

| Bounded comparison | Largest scope RMS K | Largest scope p99 K | Largest local K |
|---|---:|---:|---:|
| Early north | 0.00019366 | 0.00096780 | 0.00281480 |
| Early south | 0.00003017 | 0.00008216 | 0.00104495 |
| Developed north | 0.00009736 | 0.00040164 | 0.00234562 |
| Developed south | 0.00004523 | 0.00018842 | 0.00215223 |

Main-model loops take 1145.088 s; fresh-control loops 242.265 s; four bounded
quarter-day loops 44.742 s. Production invocation including setup, output,
source snapshots and checks takes **1589.846 s (26.50 minutes)**. Model/control
output writing alone is 76.121 s, separate from their integration loops.
Offline response analysis takes 103.604 s. These timings include existing/new
read-only observers and host load; they are not a controlled solver benchmark.
Outputs occupy approximately **1.265 GB** before publication sealing, below
the 3 GB estimate. Final receipts retain exact later bytes. No raw data,
forcing coefficient, geometry or observational trajectory was duplicated.

**479 Python tests pass**, including an initial 43-test numerical check and
six final experiment-specific tests. The latter cover exact zero physical
diffusion with preserved polar projection, unchanged advection states under the
probe, analytical upwind quadratic dissipation, neighbour topology, static
versus fluctuating contrasts and a fixed checker stencil. Ruff lint/format
checks pass across 295 files. The sole full-suite warning is the existing
Starlette/httpx test-client deprecation. Read-only preservation and final
integrity sealing retain the earlier source/acceptance chain and both phase
archives. No frontend or shared-source changes are included.

The experiment answers the controlled question: explicit diffusion materially
smooths local fields and contributes some variance loss, but removing it does
not solve amplitude, deep-H, EOF-concentration or persistence deficiencies.
Coherence decreases yet remains excessive, while severe support-boundary
contrasts become exposed. Recommend retaining **annual24 with κ=1000 as the
direct comparison candidate**, alongside the accepted V02-R reference.

The next scientific step should be a bounded **offline audit of transport-support
and artificial-reservoir temperature continuity**, using these retained fields,
source tendencies and symmetric observational footprints around the high-contrast
cells. It should establish which sharp structures reflect unsupported transport,
prescribed forcing and boundary representation before selecting another physical
experiment. No boundary correction, new experiment, diffusivity tuning,
surface-damping change, subsurface memory or stochastic fit was started.

## Controlled definition and immutable inputs

The [configuration](../configs/v03d_zero_diffusion.toml) is checked against the
entire V03-B2 configuration: only κ and the independent output directory differ.
Reuse the existing annual24 intercept-free turbulent/Ekman coefficients and
dimensionless PC histories by reference, without fitting or materializing any
new atmospheric products. Surface damping, physical constants, fixed
geographically varying late-winter H, CNES/E3 mean circulation, mean advection,
paired vertical exchange, zero incoming subsurface anomaly, artificial boundary
treatment and unsupported-fringe conventions are unchanged. Variable Ekman
advection remains off. [Notation](notation.md) distinguishes fixed-layer Θ′
from surface SST and physical volume from depth-integrated transport.

Both trajectories begin exactly at zero on 1 February 1979. Sixty continuous
real-calendar intervals February 1979–January 1984 end on 1 February 1984, giving
61 monthly endpoints. Each main month receives its own κ=0 control's float64
before/after endpoints using original physical-time interpolation; no V03-B2
boundary histories are reused. The shared immutable zero initial fields may
be referenced in the index because their values and geometry are identical;
all subsequent states are independently evolved.

An experiment-specific factory reuses the existing monthly runner and zero-scales
only its diffusion matrix, line matrix and physical face conductances. All are
checked to be exactly zero, as is the face-exchange operator on a nonconstant
probe field. Active cells, thermal mapping, cell areas and scalar volumes are
checked unchanged. The original shared-polar thermal degree of freedom remains.
No shared source file, default setting, circulation geometry or prior scientific
product is modified.

The historical `horizontal_diffusion` increment channel also contains the
native representation's polar projection. Every new month verifies it equals
the separately saved `native_cap_projection` **exactly**. Physical horizontal
diffusive transport is zero; that does not require polar projection or numerical
advection dissipation to be zero. Projection is retained once, not clipped or
counted twice.

## Numerical and physical verification

Retain half-day Crank–Nicolson with A–B–A Strang splitting, advective CFL 0.25,
CG relative tolerance 1e−14 and all original physical residual, signed transport,
cellwise and heat-budget guards. Run the established early February 1979 and
developed February 1980 half-day versus quarter-day comparisons in both
hemispheres. Both sides use the same fresh half-day control endpoints, exactly
as in V03-B2. Quarter-day states never replace production states.

Original limits apply separately at every common completed half-day endpoint
and original scope: area RMS≤0.005 K, p99≤0.01 K, local maximum≤0.05 K.
There are 56/58 physical comparison times in February 1979/1980. Solver selection,
thresholds, clipping, filtering and compensating diffusion are not varied.

The existing monitors retain all split-stage extrema, neighbouring-cell
roughness, gradient RMS, squared norms and approximate high-mode projections.
The latter depend on each configuration's implicit operator and must not be
treated as identical spatial checkerboard eigenmodes between κ=1000 and 0.
Independent completed-month diagnostics therefore also examine cardinal
temperature differences and complete 2×2 alternating contrasts,
`(T00−T01−T10+T11)/4`, on the original computational grid. Longitude copies of
the shared pole are excluded from these texture statistics. The texture
measures can respond to genuine fronts or forcing structure as well as
numerical artifacts; temporal refinement and spatial-resolution limitations
remain distinct.

## Statistical and quadratic methods

Reuse [O02](o02_statistical_evaluation.md)'s 22,052 common footprints, sparse
physical-volume observation operator, active-overlap area weights, region/H-bin
definitions, population variance normalization, local/regional lag correlations,
original observed EOF basis and fixed distance/direction pair lists. Initialization
is excluded from the 60-endpoint primary statistics. Model integration-month
labels, rather than endpoint calendar months, define seasonal treatment.
Argo A/B are the original February 2008–January 2013 and February 2013–January 2018
samples with the original observational convention/climatology; these are
nonsimultaneous statistical comparisons, not matched-period hindcast skill.

Compare both full models and both controls. Retain regional/local variance,
H-bin deficits, variance-pattern correlations and RMS differences, absolute
EOF eigenvalues in K² and explained fractions, observed-basis projection,
lags 1–12 persistence, anomaly distributions, distance-binned coherence and the
limited own-window seasonal-removal/first 12-month exclusion sensitivities.
Original observational EOF/coherence products are reused by reference.

Original O02 spatial pairs preserve the aggregated-footprint comparison,
including their shortest distance bins. Additional **all cardinal neighbours**
on the computational grid and on retained common footprints quantify adjacent
differences, with product-of-area pair weights. Native distance bins use only
these adjacent pairs and are explicitly not the original all-distance O02
sampling design. Comparisons of native and aggregated quadratic or texture
quantities must respect the changed observation scale.

Reuse [V03-C](v03c_temperature_variability_budget.md)'s exact monthly identity:
`ΔT = sum(actual process increments) + residual`,
`Δ(T²/2) = (T1+T0)/2 * [sum(increments)+residual]`.
Saved interval-mean K/day fields are multiplied by exact calendar days. Retain
all six original processes and closure residual; at κ=0 the historical diffusion
channel is exclusively the separately verified polar projection. Repeat about
the fixed own 60-endpoint local mean without changing physical increments.
Aggregate states and increments linearly **before** forming common-footprint
products. Separate physical-grid/common-footprint and area/volume-weighted
normalizations; normalized allocations have units K², unnormalized integrals
K²m²/K²m³. The quadratic temperature measure is not heat content in J.

These are finite-interval endpoint allocations, not exact instantaneous process
variance production or a decomposition of time-averaged local variance.
Monthly midpoint signs need not satisfy instantaneous dissipative sign rules.
The original diffusion allocation does not predict the variance gained by
removing diffusion: the entire trajectory, forcing alignment, damping,
advection, exchange and boundary temperatures change together. Full-model and
control-to-control effects need not be additive or independent.

## Compact advection quadratic diagnostics

A read-only extension of the existing cell probe returns identical RHS/state
values while accumulating scalar quadratic work. For actual supported transport
cells, let `G=0.5 sum(V T²)` and `W=sum(V T RHS)`. At each original RK RHS
evaluation retain:

- external quadratic flux `B=−0.5 sum_open(F_out q_face²)`;
- divergence contribution `C=+0.5 sum(D T²)`;
- inflow mixing defect `I=0.5 sum_open(min(F_out,0)(T_cell−T_in)²)`;
- internal spatial flux defect `S=W−B−C−I`.

Integrate those scalar rates using the actual SSP-RK2 stage weights/substep
durations. The temporal quadrature defect is actual `ΔG` minus integrated W.
Together B+C+I+S+temporal defect close to actual advective ΔG. Units are K²m³;
divide by original full physical volume for normalized K². These diagnostics
separate boundary mixing, internal spatial flux discretization and RK quadratic
effects, without assigning a fitted numerical diffusivity. Individual MUSCL/RK
defects need not be negative. No extra internal state arrays are saved.
Original V03-B2 did not retain these RHS scalar products; its saved stage
norms support net advection changes, not retrospective separation of those
defects. Physical and numerical diffusion are not conflated.

Actual A-stage quadratic changes and month-midpoint allocations generally
differ: each split operator acts on the evolving within-month state. Their
difference is not a closure residual, and neither is a unique attribution of
the time-averaged variance.

## Retention and execution provenance

Independent products are under
[the V03-D directory](../runs/scientific_analysis/v03d_zero_diffusion/).
Preflight records a **3 GB upper output estimate**, **15–30 minute production/
verification estimate**, additional 2–6 minutes analysis and 2.5 GB memory estimate,
with actual free bytes. Follow [M01](m01_storage_cleanup_completion.md): preserve
full-precision monthly endpoints, actual integrated increments, compact scalar
physical/numerical ledgers, four bounded reference windows and at most three
PNG/PDF figure families. Do not duplicate geometry, forcing slopes, pressure
EOFs/PC histories, Argo or existing trajectories. No Cesium product is generated.

Read-only V03-C/V03-B2 verification passes before preparation; the inherited
preservation inventory contains 16,697 records. Execution source snapshots are
archived independently of final analysis/publication sources. During production,
analysis is drafted outside the live Python package to keep every monthly
execution fingerprint tied to the unchanged production snapshot. Historical
manifests, prior failed attempts and original acceptance decisions are retained.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_v03d_zero_diffusion.py prepare --prior-log /tmp/v03d-prior-verification.log
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_v03d_zero_diffusion.py production
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_v03d_zero_diffusion.py analyze
.venv/bin/python experiments/run_v03d_zero_diffusion.py finalize
.venv/bin/python experiments/run_v03d_zero_diffusion.py verify
```

Preparation/production/analysis refuse existing outputs unless an explicit,
hash-verified recovery plan accounts for the original attempt. Verification is
read-only. No additional sensitivity or parameter sweep is authorized here.
